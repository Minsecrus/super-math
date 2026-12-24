# 第 5 章 连续介质力学与弹性理论：应力张量、本构律与守恒律

> [!TIP] 形变梯度几何、客观性公理与非凸变分微结构
> 本章将三维连续体变形写成保持定向的嵌入流，推导客观性公理与 Cauchy/Piola–Kirchhoff 应力平衡，在弱形式下完整证明线性弹性 Korn 不等式适定性，再深入非线性弹性中多凸性、Ball 存在性、相变微结构 Young 测度及薄板薄壳 $\Gamma$-收敛降维。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 5.1 形变几何、应力张量与材质客观性

- TODO：物质/空间坐标、形变梯度 $F = \nabla\varphi$、Cauchy–Green 右张量 $C = F^T F$ 与极分解。
- TODO：Cauchy 四面体定理推出对称应力张量 $\sigma$，Piola 变换推出名义应力 $P = J\sigma F^{-T}$；Frame-Indifference 迫使超弹性势能仅依赖 $C$（各向同性仅依赖不变量 $I_1, I_2, I_3$）。

## 5.2 线性弹性、Korn 不等式与弹性波

- TODO：无穷小应变 $e(u) = \frac{1}{2}(\nabla u + \nabla u^T)$、Navier–Lamé 算子与 Saint-Venant 相容性。
- TODO：第一/第二 Korn 不等式严格证明（利用 Lions 引理 $H^{-1}$ 刻画，结合 Lax–Milgram 确立弱解存在唯一）；P/S 体波与 Rayleigh 表面波色散关系。

## 5.3 非线性弹性：拟凸性、Ball 多凸性与微结构

- TODO：为何经典凸性与客观性及 $\det F \to 0^+ \implies W \to +\infty$ 冲突；秩一凸 $\Leftarrow$ 拟凸 $\Leftarrow$ 多凸 $\Leftarrow$ 凸严格蕴含链（Šver\'ak 反例说明秩一凸不蕴含拟凸）。
- TODO：Ball 存在性定理（利用余因子行列式 $\operatorname{cof} F$ 与 $\det F$ 弱连续性，回调卷三·第 20 章 div–curl 引理）。
- TODO：晶体马氏体相变双井势与 Young 测度层状微结构；Friesecke–James–Müller 几何刚性定理与 Föppl–von K\'arm\'an 板壳 $\Gamma$-收敛降维。

## 5.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 编写 2D 平面应变线性弹性 P1 有限元求解悬臂梁挠度，以及可压缩 Neo-Hookean 超弹性 Newton–Raphson 大形变求解器（监测 $\det F > 0$）。
- TODO（习题，对应 `_sol_05.tex`）：(1) 易：证明角动量守恒推出 Cauchy 应力张量对称；(2) 易：计算各向同性不可压 Neo-Hookean 棒单轴拉伸应力–伸长率关系；(3) 中：验证 $\det F$ 与 $\operatorname{cof} F$ 是散度形式（Null Lagrangians）并推出弱连续性；(4) 中：用 Korn 不等式证明混合边值线性弹性解存在唯一；(5) 难：证明刚体旋转群 $\mathrm{SO}(3)$ 迫使任何客观非恒定势能无法为真凸；(6) 编：验证 2D P1 弹性单元在纯弯曲下的剪切锁死（Shear Locking）与网格加密误差阶。
