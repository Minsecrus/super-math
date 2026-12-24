# 第 13 章 公理化量子场论：Wightman 公理、Osterwalder–Schrader 重构与散射

> [!TIP] 在缓增分布与欧氏随机场之间建立严格相对论量子场公理桥梁
> 本章将狭义相对论对称性与量子力学公理结合，说明为何场不能是逐点算子而必须是算子值缓增分布（卷三·第 9 章），系统建立 Wightman 闵可夫斯基公理（CPT 与自旋–统计定理）、Osterwalder–Schrader 欧氏公理及 Wick 旋转重构定理，并以 Haag–Kastler 代数网呈现 Reeh–Schlieder 真空纠缠与 Unruh/Bisognano–Wichmann 热效应。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 13.1 Poincaré 群表示、自由场与 Wightman 公理

- TODO：Wigner 诱导表示分类（质量 $m > 0$ 与 $m = 0$ 小群 $\mathrm{SO}(3)/\mathrm{ISO}(2)$、自旋与螺旋度）；自由标量/Dirac 场的 Fock 构造与类空微因果性。
- TODO：Wightman 公理（Gå rding 域、谱条件、Poincaré 协变、局域性、真空循环唯一）；Wightman 重构定理（从 $n$-点分布重建 Hilbert 空间）。
- TODO：Bargmann–Hall–Wightman 解析管域延拓、Jost 点以及 CPT 定理与自旋–统计定理完整证明主干。

## 13.2 Osterwalder–Schrader（OS）欧氏公理与 Wick 旋转

- TODO：Schwinger 欧氏分布与 OS 公理（缓增性、欧氏不变、反射正性 OS Positivity、对称性、簇性）。
- TODO：OS 重构定理完整构造（从半空间检验函数商空间建物理 Hilbert 空间，时间平移生成正自伴哈密顿量 $H \ge 0$）；与 Nelson 欧氏 Markov 场的等价与差异。

## 13.3 Haag–Ruelle 散射与代数 QFT（AQFT）

- TODO：Haag 无相互作用定理（为何相互作用场与自由场在等时正则对易下不能酉等价，印证第 7 章 Stone–von Neumann 失效）。
- TODO：Haag–Ruelle 散射理论与 LSZ 约化公式；Haag–Kastler 局域 von Neumann 代数网公理。
- TODO：Reeh–Schlieder 真空循环分离定理（局域区域可近似生成任意全局态）与 Bisognano–Wichmann 定理（Rindler 楔区模流 = Lorentz 助推 $\Rightarrow$ Unruh 温度，回调第 10 章 KMS 态）。

## 13.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy) (a) 在 2D 周期环面构造离散自由欧氏标量场（$(-\Delta+m^2)^{-1}$）协方差矩阵，数值检验跨反射超平面的 OS 反射正性 Gram 矩阵全部特征值 $\ge 0$ 及大距离指数簇性衰减；(b) 验证 1D Klein–Gordon 等时对易子与类空两点函数在光锥外的指数尾部（说明为何 Reeh–Schlieder 与因果律兼容）。
- TODO（习题，对应 `_sol_13.tex`）：(1) 易：验证 4D 自由标量两点 Wightman 分布对类空分离实对称且零对易；(2) 易：计算二维自由标量场欧氏传播子 $K_0(m|x|)/(2\pi)$ 并验证其满足 $(-\Delta+m^2)G = \delta$；(3) 中：证明 $S(x) = e^{-x_0 H}$ 收缩半群性质（OS 反射正性 + 时间平移）；(4) 中：用谱条件与管域边缘解析性证明 Reeh–Schlieder 证明关键引理；(5) 难：证明自由场中 $m > 0$ 与 $m' \neq m$ 两个等时 Fock 表示酉不等价（Haag 定理雏形）；(6) 编：数值计算 1D 自由格点链半链纠缠谱，直接验证 Bisognano–Wichmann 模哈密顿量权重呈线性斜坡 $j \cdot \varepsilon$。
