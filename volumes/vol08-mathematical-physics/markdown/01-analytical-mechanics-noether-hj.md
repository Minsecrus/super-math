# 第 1 章 Lagrange 与 Hamilton 力学、Noether 定理与 Hamilton–Jacobi 理论

> [!TIP] 用变分原理与辛相空间统一经典力学对称性与守恒律
> 本章在变分法（卷三·第 15 章）与辛流形（卷五·第 8 章）之间建立经典力学的完整表述：位形切丛 $TQ$ 上的 Lagrange 力学、连续对称性与 Noether 守恒荷、余切丛 $T^*Q$ 上的正则变换，以及导向半经典量子化的 Hamilton–Jacobi 方程与作用量–角变量。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 1.1 Hamilton 原理、约束与 Noether 定理

- TODO：固定端点作用量变分与 Euler–Lagrange 方程协变性（广义坐标不变）。
- TODO：完整约束（Lagrange 乘子法）与非完整约束（d'Alembert–Lagrange 原理 vs 变分约束陷阱，呼应卷五·第 2 章 Frobenius 不可积）。
- TODO：Noether 第一定理（全局连续对称群 $\Rightarrow$ 守恒流/荷，含动量、角动量、能量与 Kepler 问题隐藏对称性 Laplace–Runge–Lenz 向量）；Noether 第二定理预告（局部规范对称性导致恒等式，衔第 16 章）。

## 1.2 Legendre 变换、Poisson 括号与刚体 Euler 方程

- TODO：超正则拉格朗日量下的 Legendre 微分同胚、Hamilton 方程与 Liouville 相体积守恒定理。
- TODO：四类正则变换生成函数（$F_1, F_2, F_3, F_4$）与辛矩阵群 $\mathrm{Sp}(2n,{\mathbb{R}})$。
- TODO：李–Poisson 括号、Euler–Poinsot 刚体自由旋转与中间轴 Dzhanibekov 不稳定性（回调卷五·第 8 章动量映射约化）。

## 1.3 Hamilton–Jacobi 方程与作用量–角变量

- TODO：Hamilton 主函数 $S(q, P, t)$ 与特征函数 $W(q, P)$；分离变量法求解 Kepler 轨道与简谐振子。
- TODO：Liouville–Arnold 定理的物理表述（$n$ 个对合首次积分 $\Rightarrow$ 不变环面 $\mathbb{T}^n$）、绝热不变量与 Poincaré–von Zeipel 微扰共振小分母障碍（衔接卷三·第 14、19 章 KAM）。

## 1.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (SciPy/NumPy) 实现 RK4 与 Störmer–Verlet 辛积分对比 Kepler 轨道长期能量/Runge–Lenz 漂移，绘制双摆 Poincaré 截面与刚体多面体进动轨线。
- TODO（习题，对应 `_sol_01.tex`）：(1) 易：验证非完整滚动圆盘满足 d'Alembert 方程但不满足 vakonomic 变分方程；(2) 易：用 Noether 定理从旋转/时间平移导出守恒量；(3) 中：验证 $SO(3)$ 生成元的 Runge–Lenz 向量 Poisson 括号代数；(4) 中：用 Hamilton–Jacobi 方程求二维各向异性振子作用量–角变量；(5) 难：证明刚体中间主轴旋转的 Lyapunov 不稳定性；(6) 编：数值对比长时积分下非辛 RK4 与辛 Störmer–Verlet 的作用量绝热不变量保持。
