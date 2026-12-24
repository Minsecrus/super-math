# 第 6 章 动理学理论：Boltzmann/Landau/Vlasov 方程与 H-定理

> [!TIP] 以相空间介观分布函数架通微观粒子牛顿力学与宏观流体方程
> 本章呈现 Hilbert 第六问题的核心数学主干：从 $N$-体 Liouville 方程经 BBGKY 层级走向 Boltzmann 硬球碰撞（Lanford 定理），证明 H-定理与熵耗散/次椭圆收敛（Villani），在 Landau 方程上展示 Fisher 信息单调性突破，并在无碰撞等离子体侧建立 Vlasov–Poisson 平均场极限与 Landau 相混合阻尼。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 6.1 BBGKY 层级、Boltzmann 方程与 Lanford 定理

- TODO：硬球碰撞几何、Boltzmann 碰撞算子 $Q(f, f)$、Grad 角截断与软/硬势分类。
- TODO：Boltzmann–Grad 极限（$N \to \infty, \varepsilon \to 0, N\varepsilon^{d-1} \to \ell^{-1}$）、BBGKY 树展开与 Lanford 短时严格推导（附时间反演箭头如何从混沌初始假设中涌现）。
- TODO：碰撞不变量（$1, v, |v|^2$）、Boltzmann H-定理（$\frac{\mathrm{d}}{\mathrm{d} t} \int f\ln f \le 0$）、Maxwellian 平衡态唯一性及 DiPerna–Lions 重正化弱解。

## 6.2 Landau 方程、Fisher 信息与亚热化（Hypocoercivity）

- TODO：放牧碰撞极限（Grazing Collision Limit）导出 Landau–Fokker–Planck 算子；库仑势奇性与 Guillen–Silvestre 证明 Fisher 信息沿 Landau 流单调递减（全球光滑性里程碑）。
- TODO：Villani 亚热化（Hypocoercivity）框架：退化扩散算子与输运项交换子产生全相空间指数收敛率（与卷十·第 15 章欠阻尼 Langevin 联动）。

## 6.3 流体动力学极限：Chapman–Enskog 与 Hilbert 展开

- TODO：Knudsen 数 $\mathrm{Kn} \to 0$ 的 Hilbert 展开导出可压 Euler 方程，Chapman–Enskog 展开计算粘性与热导率。
- TODO：Bardos–Golse–Levermore（BGL）项目与不可压 Navier–Stokes–Fourier 严格重正化极限（Golse–Saint-Raymond）。

## 6.4 Vlasov–Poisson 方程、平均场与 Landau 阻尼

- TODO：Dobrušin Wasserstein 稳定性导出 Vlasov 平均场极限（回调卷十·第 16 章最优传输）。
- TODO：Penrose 线性稳定性条件与线性/非线性 Landau 阻尼（Mouhot–Villani 借助 Gevrey 正则性证明相空间丝化振荡与宏观电场指数衰减）。

## 6.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/FFT) 实现 (a) 1D1V Vlasov–Poisson 时间分裂半拉格朗日求解器，精确验证线性 Landau 阻尼指数衰减率与非线性粒子俘获回弹；(b) DSMC 蒙特卡洛（Bird 算法）模拟 0D 空间齐次 Boltzmann 气体从双峰态弛豫至 Maxwellian 并监测 H-泛函单调下降。
- TODO（习题，对应 `_sol_06.tex`）：(1) 易：验证 Boltzmann 碰撞算子对 $1, v, |v|^2$ 零正交并证 H-定理等号仅在 Maxwellian 处取得；(2) 易：计算空间均匀 BGK 松弛模型精确解；(3) 中：由 Hilbert 展开一阶矩闭合导出可压 Euler 方程组；(4) 中：用 Fourier 变换推导 1D 线性化 Vlasov–Poisson 色散关系与 Penrose 判准；(5) 难：证明自由输运加库仑核的二维 Dobrušin 弱稳定性（含 Lipschitz 截断）；(6) 编：复现 1D1V 双流不稳定性增长率并与色散方程根比较。
