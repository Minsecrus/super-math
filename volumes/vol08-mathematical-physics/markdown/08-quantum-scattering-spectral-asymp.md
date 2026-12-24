# 第 8 章 量子散射理论：波算子、S-矩阵与半经典渐近

> [!TIP] 用自由动力学与相互作用演化的渐近比较刻画散射截面与共振
> 本章在卷三·第 21 章短程散射共振极点基础上聚焦量子力学与半经典极限：M\o ller 波算子的存在与渐近完备性（Cook 判准、Kato–Birman 与 Enss 几何法）、多通道 N-体散射、S-矩阵/Jost 函数/Levinson 定理，以及 $\hbar \to 0$ 时的 Egorov 对应、Gutzwiller 周期轨道迹公式与量子遍历性。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 8.1 波算子、渐近完备性与 RAGE 定理

- TODO：M\o ller 波算子 $\Omega_\pm = \mathrm{s\text{-}}\lim_{t\to\mp\infty} e^{itH}e^{-itH_0}P_{\mathrm{ac}}(H_0)$ 的等距性与交织关系 $H\Omega_\pm = \Omega_\pm H_0$。
- TODO：Cook 判准（短程势 $|x|^{-1-\varepsilon}$ vs 库仑势 Dollard 修正波算子）；Kato–Birman 迹类微扰定理与 Enss 几何相空间分离证明渐近完备性。
- TODO：RAGE 定理（点谱 = 束缚态空间、连续谱 = 逃逸态空间）与 Mourre 正交换子估计排除奇异连续谱。

## 8.2 S-矩阵、分波展开、Jost 函数与 Levinson 定理

- TODO：散射算子 $S = \Omega_+^*\Omega_-$ 幺正性、Lippmann–Schwinger 积分方程、Born 近似与光学定理（总截面与前向振幅虚部关系）。
- TODO：中心势径向分波展开、Jost 函数 $f_\ell(k)$ 解析延拓、Breit–Wigner 共振极点（回调卷三·第 21 章）与 Levinson 定理（$\delta_\ell(0) - \delta_\ell(\infty) = \pi n_\ell$）。

## 8.3 半经典量子化、周期轨道迹与量子遍历性

- TODO：Weyl 量子化与 $\hbar \to 0$ Egorov 定理（量子 Heisenberg 演化逼近经典 Hamilton 流，衔卷三·第 18 章）。
- TODO：Weyl 谱计数律与 Bohr–Sommerfeld–Maslov 量子化；Gutzwiller 周期轨道迹公式启发推导。
- TODO：Šnirel'man–Zelditch–Colin de Verdière 量子遍历性（QE）与量子唯一遍历性（QUE，衔接卷六·第 11、13 章双曲曲面）。

## 8.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 用传递矩阵法求 1D 双势垒共振透射峰复能量极点并对照 Breit–Wigner 宽度，求解 2D Bunimovich 体育场台球与圆形台球高频特征函数以视觉对比可积 vs 混沌本征态与疤痕（scarring）效应。
- TODO（习题，对应 `_sol_08.tex`）：(1) 易：算 1D 方势阱精确 Jost 函数、S-矩阵极点与 Levinson 定理；(2) 易：验证 Cook 判准为何在 $V(r) \sim r^{-1}$ 库仑尾失效；(3) 中：证明光学定理与 Born 一阶振幅满足微扰幺正性；(4) 中：用 RAGE 定理证绝对连续谱初态在任意紧球内时间平均趋于 $0$；(5) 难：推导 1D 散射时间延迟（Eisenbud–Wigner 公式）$\tau(E) = 2\hbar\delta'(E)$；(6) 编：数值计算 3D Yukawa 势 $\ell=0$ 相移验证 Born 近似高频精度。
