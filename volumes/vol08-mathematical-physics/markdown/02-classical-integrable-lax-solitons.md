# 第 2 章 经典可积系统：Lax 对、反散射法与孤子方程

> [!TIP] 无限维相空间中的隐藏守恒律、等谱变形与代数曲线
> 本章将有限维 Liouville 可积推广至 KdV、mKdV、sine-Gordon、聚焦 NLS 与 Toda 格等非线性波动方程，完整展示 Lax 等谱变形、Zakharov–Shabat 零曲率、反散射变换（IST）、Riemann–Hilbert 最速下降渐近以及 Hirota $\tau$-函数与 Sato Grassmannian。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 2.1 Lax 对、双哈密顿递归与 AKNS 零曲率

- TODO：Lax 方程 $\dot{L} = [M, L]$ 与无穷多项等谱守恒律 $\operatorname{Tr}(L^k)$；KdV 显式 $L = -\partial_x^2 + u$ 与 $M = -4\partial_x^3 + 6u\partial_x + 3u_x$ 推导。
- TODO：Gardner–Faddeev–Zakharov 与 Magri 双哈密顿结构（$u_t = \mathcal{D}_1 \frac{\delta H_1}{\delta u} = \mathcal{D}_2 \frac{\delta H_0}{\delta u}$）与 Lenard 递推链。
- TODO：AKNS $2\times 2$ 零曲率相容条件 $U_t - V_x + [U, V] = 0$ 统一 KdV、mKdV、sine-Gordon 与 NLS；Bäcklund 变换生成单/多孤子。

## 2.2 反散射变换（IST）与 Gel'fand–Levitan–Marchenko 方程

- TODO：一维 Schrödinger Jost 解、透射/反射系数 $a(k), b(k)$、束缚态特征值 $-\kappa_j^2$ 与规范化常数 $c_j$ 的线性时间演化。
- TODO：Gel'fand–Levitan–Marchenko（GLM）积分方程重构势函数 $u(x,t)$；无反射势（$b(k)\equiv 0$）显式给出 $N$-孤子解与双孤子弹性碰撞相移推导。
- TODO：Deift–Zhou 非线性最速下降法（Riemann–Hilbert 问题）推导长时间色散尾渐近（Painlevé II 过渡区）。

## 2.3 Toda 格、Painlevé 性质与等单值变形

- TODO：有限非周期 Toda 格的 Flaschka 变量 Lax 矩阵与 Moser 有理散射解。
- TODO：Kowalevski–Painlevé 检验（可移动极点无支点）、Painlevé 六方程（尤其 $\mathrm{P_{II}}$ 与卷七·第 11 章 Tracy–Widom 衔接）与自对偶 Yang–Mills 约化（Ward 猜想）。

## 2.4 Hirota $\tau$-函数、KP 层级与有限隙代数几何解

- TODO：Hirota 双线性算子 $D_x, D_t$、Plücker 关系与 KP 层级作为无限维 Sato Grassmannian 上的交换流。
- TODO：Burchnall–Chaundy 交换微分算子谱曲线、Baker–Akhiezer 函数与 Riemann $\theta$-函数准周期（有限隙/cnoidal）解。

## 2.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 用分裂步长/FFT 伪谱法仿真 KdV 双孤子碰撞并精确核对质量/动量/能量守恒与解析相移公式 $\Delta x$，以及有限 Toda 格 QR 等谱流数值验证。
- TODO（习题，对应 `_sol_02.tex`）：(1) 易：验证 KdV Lax 对 $[M, L]$ 恰等于 $-6uu_x + u_{xxx}$；(2) 易：由 sine-Gordon Bäcklund 变换推出单扭结（kink）与呼吸子（breather）解；(3) 中：解 $N=2$ GLM 退化核线性方程组推导双孤子表达式及渐近相移；(4) 中：验证 Toda 格 Flaschka 变换下 $L_t = [B, L]$ 并求特征值极限（散射粒子渐近速度）；(5) 难：证明 KdV 相似约化导出 Painlevé II 方程；(6) 编：数值实现 1D NLS 亮孤子碰撞并追踪前三项守恒量漂移。
