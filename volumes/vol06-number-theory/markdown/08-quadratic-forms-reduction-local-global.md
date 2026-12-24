# 第 8 章 二次型约化、Hasse–Minkowski 局部整体原理与 Siegel 质量公式

> [!TIP] 从 Gauss 二元型约化到全部完备化上的局部–整体合流
> 本章将代数（对称双线性型与 Witt 环，回调卷四·第 1 章）、局部域（第 1 章 ${\mathbb{Q}}_p$ 与 Hensel 引理）与几何数论（第 7 章 Minkowski 约化）汇合：完整证明 Hasse–Minkowski 局部–整体定理，剖析二元整二次型 Gauss 复合与类群，进而抵达 Smith–Minkowski–Siegel 质量公式与 Niemeier 24 维偶幺模格分类。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 8.1 二元整二次型 Gauss 约化与复合律

- TODO：正定二元整二次型 $ax^2+bxy+cy^2$ 的 $\mathrm{SL}_2({\mathbb{Z}})$ 约化条件（$|b|\le a\le c$）与唯一性；类数 $h(D)$ 有限性与 ${\mathbb{Q}}(\sqrt{D})$ 窄理想类群同构。
- TODO：Gauss 复合律（Bhargava $2\times 2\times 2$ 立方体视角！）与不定二次型循环约化（Pell 方程与连分数周期，衔第 9 章）。

## 8.2 高维 Minkowski 约化与偶幺模格

- TODO：正定 $n$ 元二次型 Minkowski 约化域与固定行列式等价类有限性（利用第 7 章逐次极小）。
- TODO：幺模格符号差约束（偶正定幺模格存在 $\iff 8 \mid n$）；$n=8$ 唯一为 $E_8$，$n=16$ 为 $E_8^2$ 与 $D_{16}^+$，$n=24$ 恰有 24 个 Niemeier 格（含唯一无根格 Leech $\Lambda_{24}$）。

## 8.3 Hilbert 符号与 Hasse–Minkowski 定理

- TODO：局部域上 Hilbert 符号 $(a, b)_v \in \{\pm 1\}$ 显式公式（含 $p=2$ 特殊分支！）、双线性性与 Hilbert 互反律 $\prod_v (a, b)_v = 1$。
- TODO：Hasse–Witt 不变量与 ${\mathbb{Q}}_p$ 二次型完全分类；Hasse–Minkowski 定理（$Q(x)=0$ 在 ${\mathbb{Q}}$ 有非平凡解 $\iff$ 在 ${\mathbb{R}}$ 与一切 ${\mathbb{Q}}_p$ 有解）完整证明（二/三/四元到一般 $n$ 元归纳）。
- TODO：推论：Legendre 三平方和定理（$n \neq 4^a(8b+7)$）、Lagrange 四平方和定理；以及作为对比为何三次曲线 Selmer 方程 $3x^3+4y^3+5z^3=0$ 破坏局部–整体原理（预告第 14 章 $\mathrm{III}$ 群）。

## 8.4 属（Genus）、Siegel 质量公式与 Tamagawa 数

- TODO：整数型属（Genus）划分与自同构群加权质量 $\sum_{[L]\in \mathrm{gen}} |\operatorname{Aut}(L)|^{-1}$；局部 $p$-进表示密度 $\alpha_p$ 与 Smith–Minkowski–Siegel 质量公式（算例核验 $n=8$: $\frac{1}{|W(E_8)|} = \frac{1}{696729600}$ 与 $n=24$ 巨大分数）。
- TODO：Adèle 正交群 Tamagawa 数 $\tau(\mathrm{SO}(Q)) = 2$ 与 Siegel–Weil 公式概览（衔接第 10 章 Adèle 与第 13 章 $\theta$-级数）。

## 8.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (SymPy/Fraction) (a) 枚举指定负判别式 $D$ 全部本原正定约化二元二次型，核验类数与 Dirichlet 类数公式及 Bhargava 立方体复合乘法表；(b) 实现精确 Hilbert 符号 $(a, b)_p$（含 $p=2$）并检验互反律与 Hasse–Minkowski 解判定；(c) 计算 $n=8, 16, 24$ 偶幺模格 Siegel 质量公式精确有理数。
- TODO（习题，对应 `_sol_08.tex`）：(1) 易：求判别式 $D = -23$ 的全部约化二元型并验证类群 $\cong {\mathbb{Z}}/3{\mathbb{Z}}$；(2) 易：用 $p$-进 Hilbert 符号判定 $x^2 + y^2 - 3z^2 = 0$ 在 ${\mathbb{Q}}_2, {\mathbb{Q}}_3$ 的可解性；(3) 中：验证 $p=2$ 时 Hilbert 符号公式 $(a, b)_2 = (-1)^{\varepsilon(a)\varepsilon(b) + \alpha\omega(b) + \beta\omega(a)}$ 的互反性；(4) 中：用 Hasse–Minkowski 完整推导 Legendre 三平方和判准；(5) 难：证明偶正定幺模格必满足 $8 \mid n$（用 $\theta$-函数模变换 $\tau \mapsto -1/\tau$ 与 $\tau \mapsto \tau + 1$）；(6) 编：验证 $n=16$ 时 $\frac{1}{|W(E_8)|^2 \cdot 2} + \frac{1}{|\operatorname{Aut}(D_{16}^+)|}$ 精确等于 Siegel 质量。
