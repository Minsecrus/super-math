# 第 21 章 现代辛拓扑深入：Floer 同调、Lagrangian 交截与 Fukaya $A_\infty$-范畴

> [!TIP] 无限维回路空间上的 Morse 理论与伪全纯多边形代数
> 本章将第 8 章 Gromov 非挤压/Arnold 猜想导引与第 17 章 Morse 句柄理论完整推进至现代辛拓扑核心：伪全纯曲线分析基础与 Gromov 紧性、Hamiltonian Floer 同调与 PSS 同构（Arnold 猜想完整路线），以及以 Auroux 讲义为蓝本的 Lagrangian Floer 同调与 Fukaya $A_\infty$-范畴显式计算（直供卷八·第 19 章同调镜像对称）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 21.1 伪全纯曲线、能量恒等式与 Gromov 紧性

- TODO：$\omega$-驯服/相容近复结构 $J$、Cauchy–Riemann 算子 $\bar{\partial}_J u = 0$ 与辛面积–Dirichlet 能量恒等式 $E(u) = \int u^*\omega$。
- TODO：椭圆正则性、单调性引理、冒泡（Bubbling）奇点移去定理（Sacks–Uhlenbeck / Gromov）与 Gromov 稳定曲线紧性定理。
- TODO：线性化 Cauchy–Riemann 算子的 Fredholm 指标公式（Riemann–Roch + Maslov 指标，回调第 19 章）与一般 $J$ 横截性（含多覆叠球面横截性障碍与 Kuranishi/虚拟扰动简注）。

## 21.2 Hamiltonian Floer 同调与 Arnold 猜想

- TODO：可缩环路空间 $\mathcal{L}_0 M$、Novikov 覆叠与辛作用泛函 $\mathcal{A}_H$；其 $L^2$-负梯度流恰为带微扰 Floer 圆柱方程 $\partial_s u + J(\partial_t u - X_H(u)) = 0$。
- TODO：打破边界粘合证明 $\partial^2 = 0$（弱单调/半正情形）；同伦延拓链映射证明 $HF^*(M, H)$ 不依赖 $H$ 与 $J$。
- TODO：Piunikhin–Salamon–Schwarz（PSS）同构 $HF^*(M, H) \cong QH^*(M)$ 与 Arnold 猜想（非退化 Hamiltonian 微分同胚不动点下界 $\ge \sum b_k(M)$）完整主干。

## 21.3 Lagrangian Floer 同调与障碍曲率 $\mathfrak{m}_0$

- TODO：两条横截 Lagrangian 子流形 $(L_0, L_1)$ 交点生成的复形 $CF^*(L_0, L_1)$ 与全纯带条（Bigon）微分。
- TODO：盘冒泡破坏 $\partial^2 = 0$ 的障碍（对比 $S^2$ 赤道 vs 偏向球帽圆周）——$\mu^0$ 曲率项与 $FOOO$ 边界形变（Bounding Cochains / Unobstructed Lagrangians）。
- TODO：分级（Grading）与相对 Spin 结构定向（回调第 16 章 Spin 几何）确定 ${\mathbb{Z}}$-分次与符号。

## 21.4 Fukaya $A_\infty$-范畴与环面 $T^2$ 显式算例

- TODO：$A_\infty$-范畴公理（Stasheff 多面体 Associahedron $\partial \overline{\mathcal{M}}_{k+1}$ 边界分解，呼应卷四·第 20 章）与高阶乘积 $\mu^k$（计伪全纯 $(k+1)$-边形，含面积权重 $T^{\omega(u)}$）。
- TODO：扭曲复形（Twisted Complexes）、分裂闭导出范畴 $D^\pi\mathcal{F}uk(M)$、Dehn 扭转与 Picard–Lefschetz 理论；环面 $T^2$ 上直线斜率对象的完整 $\mu^1, \mu^2, \mu^3$ 显式计算（出现 Jacobi $\theta$ 恒等式与 Massey 乘积，直通卷八·第 19 章 Polishchuk–Zaslow HMS）。

## 21.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SymPy) 在二维辛环面 $T^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$（配平坦近复结构与面积 $\alpha$）上枚举任意三条有理斜率带平移的 Lagrangian 直线 $(L_0, L_1, L_2)$ 的交点与全纯三角形面积级数，自动构造 $\mu^2 : CF(L_1, L_2)\otimes CF(L_0, L_1) \to CF(L_0, L_2)$ 矩阵并验证与 Jacobi $\theta$-函数乘积公式完全吻合。
- TODO（习题，对应 `_sol_21.tex`）：(1) 易：验证辛环面 $T^2$ 上任意两条非平行直线 $L_0, L_1$ 间不存在伪全纯大圆/双角形（利用万有覆叠 ${\mathbb{R}}^2$），故 $\mu^1 = 0$；(2) 易：在 $S^2$ 上举两条均分面积的大圆 vs 一大一小两纬圆证明后者存在盘冒泡而导致 $HF = 0$；(3) 中：验证 $A_\infty$-关系在 $k=1,2,3$ 时的显式展开（导出 $\mu^2$ 在上同调层结合）；(4) 中：用 Gromov 能量恒等式直接证明单调性前提下无边界常量映射能量为零；(5) 难：在 $\mathbb{R}^2/{\mathbb{Z}}^2$ 算四条斜率 $(0,1,2,\infty)$ 直线的 $\mu^3$ 非平凡四边形（Massey 乘积）面积和；(6) 编：验证四元组三角形 $A_\infty$ 结合恒等式 $\mu^2(\mu^2(a,b),c) \pm \mu^2(a,\mu^2(b,c)) = 0$ 的面积幂指数对消。
