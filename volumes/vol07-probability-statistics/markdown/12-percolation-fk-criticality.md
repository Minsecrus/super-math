# 第 12 章 渗流理论、FKG/BK 不等式、随机簇模型与临界指数

> [!TIP] 研究格点局部随机连通性如何触发宏观相变与共形不变性
> 本章系统建立现代概率统计物理的核心试验场——Bernoulli 键渗流与 Fortuin–Kasteleyn（FK）随机簇模型：完整证明 FKG/BK 关联不等式、Russo 微分公式、Duminil-Copin–Tassion（2016）关于亚临界指数衰减与 $p_c = p_T$ 的极简锋利阈值证明、Kesten 平面临界点 $p_c({\mathbb{Z}}^2) = 1/2$ 定理以及 Smirnov 三角格 Cardy 公式共形不变性（衔接第 13 章 $\mathrm{SLE}_6$）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 12.1 关联不等式、锋利阈值与指数衰减

- TODO：单调递增事件、Harris–FKG 正关联不等式与平方根技巧（Square-Root Trick）；van den Berg–Kesten（BK）与 Reimer 互斥发生不等式（完整归纳证明）。
- TODO：Russo 微分公式（关键位点 Pivotals）与 Margulis–Russo 锋利阈值现象。
- TODO：Duminil-Copin–Tassion（2016）极简证明：以 $\varphi_p(S) = \sum_{x\in S, y\notin S} p{\mathbb{P}}_p(0 \xleftrightarrow{S} x)$ 证明对任意传递图 ${\mathbb{Z}}^d$（$d\ge 2$）均有亚临界团簇指数衰减与 $p < p_c \implies \chi(p) < \infty$。

## 12.2 二维平面渗流：RSW 理论与 Kesten 定理

- TODO：平面图对偶格 $({\mathbb{Z}}^2)^*$、自对偶性推出 $p_c \ge 1/2$ 与无穷团簇几乎必然唯一（Burton–Keane 适应性论点）。
- TODO：Russo–Seymour–Welsh（RSW）长方形交叉概率一致下界与完整证明 Kesten 定理 $p_c({\mathbb{Z}}^2) = 1/2$。
- TODO：临界点指数（$1$-arm/$4$-arm，Smirnov–Werner 借 $\mathrm{SLE}_6$ 得出 $\alpha_1 = 5/48, \beta = 5/36, \gamma = 43/18, \nu = 4/3$）；Smirnov 三角格位渗流 Cardy 穿越概率共形不变性定理主干。

## 12.3 随机簇（FK）模型、Potts 耦合与高维临界

- TODO：Fortuin–Kasteleyn 测度 $\phi_{p,q}$ 与 Edwards–Sokal 耦合（$q=1$ 渗流、$q=2$ Ising、$q\ge 2$ Potts，回调卷八·第 11–12 章）；Beffara–Duminil-Copin 定理 $p_c(q) = \frac{\sqrt{q}}{1+\sqrt{q}}$。
- TODO：二维随机簇模型 $1\le q \le 4$ 连续相变 vs $q > 4$ 一级相变（Duminil-Copin–Sidoravicius–Tassion）；高维 $d \ge 11$ 蕾丝展开（Lace Expansion）与平均场指数概览。

## 12.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy，快速并查集) (a) 模拟 $L\times L$ 方形格键渗流（$L=50, 100, 200$）绘制穿越概率 S-曲线验证 $p_c = 0.5$ 锋利跃迁；(b) 在三角格六角等边三角形上模拟位渗流验证 Cardy 公式 $f(x) = x$（Smirnov 线性预测）；(c) 临界点 $p=0.5$ 统计团簇尺寸分布验证幂律指数 $\tau = 187/91$。
- TODO（习题，对应 `_sol_12.tex`）：(1) 易：用 Peierls 计数证明二维键渗流 $p_c({\mathbb{Z}}^2) \ge 1/3$ 与 $p_c({\mathbb{Z}}^2) \le 2/3$；(2) 易：用对偶性证明 ${\mathbb{Z}}^2$ 上 $p = 1/2$ 时正方形左右穿越概率恒为 $1/2$（忽略边界细节）；(3) 中：证明 Harris–FKG 不等式（对依赖边数归纳）；(4) 中：证明正方形格上的无穷团簇若存在必唯一（Burton–Keane 三分叉点计数）；(5) 难：证明 Duminil-Copin–Tassion 差分不等式 $\frac{\mathrm{d}}{\mathrm{d} p}{\mathbb{P}}_p(0\leftrightarrow \Lambda_n) \ge \frac{1}{p(1-p)}\inf_S \varphi_p(S)\cdot{\mathbb{P}}_p(0\leftrightarrow\Lambda_n^c)$；(6) 编：实现 Swendsen–Wang 耦合模拟 2D $q=2, 3, 5$ 随机簇模型对比序参量连续 vs 跳变。
