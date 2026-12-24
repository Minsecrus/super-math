# 第 4 章 理想与粘性流体：Euler/Navier–Stokes 方程、涡量与 Onsager 猜想

> [!TIP] 保体积微分同胚群测地流、涡度拉伸与湍流耗散奇性
> 本章在卷三·第 20 章标度临界性与局部爆破判准基础上，补齐流体力学完整的物理–几何–分析拼图：Arnold 无限维李群测地线观点、2D Yudovich 整体适定与 3D 涡度拉伸、Prandtl 边界层与无粘极限障碍，以及 De Lellis–Székelyhidi–Isett 凸积分证明 Onsager 猜想的机制。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 4.1 不可压 Euler 方程、涡量动力学与 Arnold 几何

- TODO：Leray–Helmholtz 投影、Kelvin 环量定理、Biot–Savart 卷积恢复与 2D 涡量输运（拟能守恒）。
- TODO：Yudovich 定理（2D $\omega_0 \in L^1 \cap L^\infty$ 唯一整体解）与 3D Beale–Kato–Majda（BKM）爆破判准 $\int_0^T \|\omega\|_\infty\,\mathrm{d} t = \infty$。
- TODO：Arnold 定理：理想流体即 $\mathrm{SDiff}(M)$ 右不变 $L^2$ 测地流，附 $T^2$ 负截面曲率显式计算（Lagrangian 混沌与天气预报可预测性极限）。

## 4.2 Navier–Stokes 边界层与无粘极限

- TODO：无滑移边界条件下的涡量产生、Stokes/Oseen 低雷诺数流与 Prandtl 边界层渐近匹配（含分离奇性）。
- TODO：Kato 准则（边界厚度 $\sim \nu$ 能量耗散消失等价于 $L^2$ 无粘极限）；涡片（Vortex Sheet）Birkhoff–Rott 方程与 Kelvin–Helmholtz 不稳定性。

## 4.3 湍流标度律与 Onsager 猜想凸积分

- TODO：Kolmogorov K41 各向同性湍流假设、$k^{-5/3}$ 能谱与 $4/5$ 律（K\'arm\'an–Howarth 精确关系）。
- TODO：Constantin–E–Titi 正则性一侧证明（$u \in C^\alpha, \alpha > 1/3$ 保守能量）；De Lellis–Székelyhidi–Isett（2017）凸积分高频振荡叠加构造违反能量守恒的 $C^{1/3-}$ 弱解机制。

## 4.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/FFT) 实现 2D 周期环面 Euler/NS 涡量–流函数伪谱求解器（2/3 去混淆），仿真 Taylor–Green 涡与双涡合并，监控动能、拟能与高雷诺数下 $k^{-3}$ 拟能级串斜率。
- TODO（习题，对应 `_sol_04.tex`）：(1) 易：用 Biot–Savart 公式验证 2D 涡量守恒与点涡哈密顿方程；(2) 易：推导 Kelvin 环量定理；(3) 中：验证 $T^2$ 上 Arnold 截面曲率在多数切方向为负；(4) 中：完成 Constantin–E–Titi 交换子估计证 $\alpha > 1/3$ 能量守恒；(5) 难：推导 Kato 无粘极限边界层能量判准；(6) 编：数值对比不同粘性 $\nu$ 下 2D 自由衰减湍流的动能/拟能衰减比。
