# 第 16 章 实验设计、自适应推断与多重假设检验（FDR）

> [!TIP] 在有限样本预算下控制发现错误率并最大化统计功效
> 本章将统计决策落回有限样本与在线序贯控制：古典随机化/区组/最优实验设计（Kiefer–Wolfowitz 凸对偶等价定理），高维多重假设检验（FWER、Benjamini–Hochberg/BY FDR 鞅证与 Knockoff 滤波器），以及 2020s 统计学革新——随时有效（Anytime-Valid）e-过程非负超鞅检验与无分布假设保形预测（Conformal Prediction）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 16.1 随机化实验与最优实验设计

- TODO：Neyman 随机化推断框架、完全随机化/分层/区组设计方差分析与有限总体保守方差估计。
- TODO：线性模型信息阵 $M(\xi) = \sum w_i x_i x_i^T$；D-最优（极小广义方差）、A-最优、E-最优设计与 Kiefer–Wolfowitz 一般等价定理（回调卷十·第 11 章凸规划 KKT）。

## 16.2 多重假设检验：FWER、FDR 与 Knockoff

- TODO：Bonferroni、Holm 逐步降序、Simes 检验；Benjamini–Hochberg（BH）控 FDR 独立情形鞅论证明（回调第 2 章可选停时！）与 Benjamini–Yekutieli（BY）任意相依修正。
- TODO：Storey 自适应 $\pi_0$ 估计；Barber–Candès 固定/模型-X Knockoff 滤波器（通过反对称统计量构造对称鞅证明有限样本精确 FDR $\le q$）。

## 16.3 e-值/e-过程、随时有效推断与保形预测

- TODO：Wald 序贯概率比检验（SPRT）与传统 $p$-值随意停时（p-hacking）灾难。
- TODO：e-值（$\mathbb{E}_P[E] \le 1$）与 e-过程（非负超鞅）、Ville 极大不等式（回调第 2 章）导出随时有效置信序列（Anytime-Valid CI）与在线 FDR 控制（LORD / e-BH）。
- TODO：Vovk 分裂保形预测（Split Conformal Prediction）在仅依赖可交换性假设下的有限样本精确边缘覆盖率定理 ${\mathbb{P}}(Y_{n+1}\in C(X_{n+1})) \ge 1 - \alpha$。

## 16.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 模拟 1000 次可选窥探（Optional Peeking）对比传统 $t$-检验假阳性率飙升至 $>25\%$ 与基于 Ville 混合鞅的 e-过程严守 $\le 5\%$；(b) 实现相关特征矩阵下 BH vs BY vs 模型-X Knockoff 的经验 FDP/功效对比；(c) 在异方差回归上实测分裂保形预测覆盖率。
- TODO（习题，对应 `_sol_16.tex`）：(1) 易：验证 D-最优设计在二次多项式回归 $[-1,1]$ 上支撑点恰为 $\{-1, 0, 1\}$ 各权 $1/3$；(2) 易：证明 e-值满足 ${\mathbb{P}}(E \ge 1/\alpha) \le \alpha$ 且独立 e-值乘积仍为 e-值；(3) 中：用倒向停时鞅完整证明独立情形下 BH 过程控制 $\mathrm{FDR} \le \frac{m_0}{m} q$；(4) 中：证明分裂保形预测下界 $1-\alpha$ 与连续分数无平局上界 $1-\alpha + \frac{1}{n+1}$；(5) 难：证明 Barber–Candès Knockoff 的超级鞅引理；(6) 编：验证 Kiefer–Wolfowitz 最大预测方差在 D-最优设计处恰等于参数维数 $p$。
