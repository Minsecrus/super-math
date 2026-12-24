# 第 11 章 经典统计力学：Gibbs 测度、DLR 方程与相变存在性

> [!TIP] 在无限格点配置空间上通过条件分布相容性刻画宏观相变
> 本章严格建立经典平衡态统计力学的数学地基：以无限体 Dobrushin–Lanford–Ruelle（DLR）条件测度方程定义相与相共存，完整给出高温唯一性（Dobrushin 判准与 Koteck\'y–Preiss 团簇展开）、低温 2D Ising 相变（Peierls 等高线）、二维连续对称性不可破缺（Mermin–Wagner–Hohenberg）与 Lee–Yang 圆定理。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 11.1 无限体 Gibbs 规格、DLR 方程与变分原理

- TODO：可和相互作用势 $\Phi$、有限体边界条件 Gibbs 测度 $\gamma_\Lambda(\cdot\mid\eta)$ 与 DLR 相容性方程。
- TODO：Gibbs 测度集 $\mathcal{G}(\gamma)$ 的非空凸紧 Choquet 单纯形性质（极端 Gibbs 态 $\iff$ 尾 $\sigma$-代数平凡/空间混合）。
- TODO：气压（Pressure）热力学极限次可加性证明、比相对熵 $h(\mu\mid\nu)$ 与 Lanford–Ruelle 变分原理（衔卷七·第 7 章 Sanov 大偏差）。

## 11.2 高温唯一性、团簇展开与低温 Peierls 相变

- TODO：Dobrushin 相互影响矩阵与高温唯一性收缩判准（兼导出关联指数衰减）。
- TODO：聚合物模型与 Koteck\'y–Preiss 团簇展开绝对收敛判准（自由能高温解析性证明）。
- TODO：2D Ising 模型 Peierls 等高线论点完整证明（低温 $\mu^+ \neq \mu^-$ 自发磁化与一级相变共存）；Pirogov–Sinai 低温理论概览（非对称多基态）。

## 11.3 连续对称性与配分函数复零点

- TODO：Mermin–Wagner–Hohenberg 定理（二维 XY 与 Heisenberg 模型的连续自旋旋转对称性在任何 $T > 0$ 不自发破缺）及 Berezinskii–Kosterlitz–Thouless（BKT）涡旋准长程序。
- TODO：Lee–Yang 圆定理完整证明（铁磁 Ising 外场复变量 $z=e^{-2\beta h}$ 零点全落单位圆 $|z|=1$），据此推出 $h \neq 0$ 处自由能实解析无相变。

## 11.4 代码镜像与习题规划（待补）

- TODO（陷阱）：区分一维 Ising 模型（无相变，转移矩阵 Perron–Frobenius 严格正）与一维长程 $1/r^2$ Ising 模型（Dyson–Fröhlich–Spencer 存在 Thouless 跳跃相变）。
- TODO（代码）：Python (NumPy) 实现 2D Ising Swendsen–Wang 团簇蒙特卡洛（克服临界慢化），对比固定 $+$ vs $-$ 边界磁化双峰直方图，并精确计算 $4\times 4$ 铁磁 Ising 配分函数的 Lee–Yang 单位圆复零点分布。
- TODO（习题，对应 `_sol_11.tex`）：(1) 易：转移矩阵法求解 1D 周期 Ising 模型并验证无相变与关联长度；(2) 易：核验 2D Ising 高温下 Dobrushin 唯一性阈值下界；(3) 中：补全 2D Ising 低温 Peierls 计数界（$\#\{\text{围城长度 } L\} \le L\cdot 3^{L-1}$）；(4) 中：证明自由能对逆温度 $\beta$ 和外场 $h$ 的凸性推出不可微点至多可数；(5) 难：证明二维经典 XY 模型的 Mermin–Wagner 熵–能量竞争不等式（用慢转自旋波变换）；(6) 编：复现 $L=16,32,64$ 的 Binder 累积量交叉点精确锁定 $T_c = 2/\ln(1+\sqrt{2})$。
