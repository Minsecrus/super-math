# 第 9 章 连分数、Thue–Siegel–Roth 定理、Baker 对数线性型与 Subspace 定理

> [!TIP] 控制代数数被有理数逼近的极限定量边界
> 本章横跨丢番图逼近的三大历史高峰：古典连分数与 Khintchine 度量零一律（含 Markov/Lagrange 谱）；代数数无理度极值界 Thue–Siegel–Roth 定理（$\mu(\alpha)=2$）及其高维推广 Schmidt 子空间定理（及其对 $S$-单位方程的震撼应用）；以及能给出**有效**上界的超越数论核心——Baker 对数线性型定理（解决虚二次域类数 1 问题）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 9.1 连分数、Hurwitz 定理与 Khintchine 度量理论

- TODO：Dirichlet 鸽巢逼近、Legendre 连分数最佳逼近判准与 Hurwitz 定理（最优常数 $1/\sqrt{5}$ 由黄金比例 $\varphi$ 达到）。
- TODO：Lagrange 谱（$< 1/3$ 离散部分由 Markov 三元组 $x^2+y^2+z^2=3xyz$ 刻画）；Lagrange 周期连分数定理与 Pell 方程 $x^2 - dy^2 = 1$ 最小解算法。
- TODO：Khintchine 零一律与 Duffin–Schaeffer 猜想（Koukoulopoulos–Maynard 2019 定理陈述）。

## 9.2 Liouville 界、Thue–Siegel–Roth 定理与 Schmidt Subspace 定理

- TODO：Liouville 不等式（含 Liouville 超越数构造）；Thue–Siegel–Roth 定理（任意无理代数数 $\alpha$ 对任 $\varepsilon > 0$ 仅有有限 $p/q$ 使 $|\alpha - p/q| < q^{-2-\varepsilon}$）完整主干：Siegel 引理造多变量辅助多项式（回调第 7 章）、指标（Index）下界、Roth 引理非零性（替代 Dyson 引理）与导出矛盾。
- TODO：为何 Roth 定理是**无效（Ineffective）**的（无法从证明算出最大反例分母界！），对照第 9.3 节 Baker 有效界。
- TODO：Schmidt Subspace 定理（高维线性型乘积界）与三大经典推论：Thue 方程、$S$-单位方程 $u_1+\cdots+u_n = 1$ 有限性与 Mahler 型丢番图方程。

## 9.3 超越数论与 Baker 对数线性型

- TODO：Hermite–Lindemann（$e^\alpha$ 超越，涵括 $e, \pi$ 超越性）、Lindemann–Weierstrass 与 Gelfond–Schneider 定理（Hilbert 第七问题，如 $2^{\sqrt{2}}$）。
- TODO：Baker 定理（$\Lambda = b_1\ln\alpha_1 + \cdots + b_n\ln\alpha_n \neq 0$ 的显式有效下界 $|\Lambda| > B^{-C}$）；应用：有效解 Thue 方程与虚二次域类数 $h(D)=1$ 的九个 Heegner 数完全确定（Baker–Stark–Heegner）。

## 9.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (使用 `decimal`/精确有理数) (a) 计算 $\sqrt{d}$ 周期连分数与 $d=61, 109$ 的巨大 Pell 方程最小解；(b) 生成 Markov 树前 20 个三元组核验 Lagrange 逼近常数趋向 $1/3$；(c) 数值检验 $2^{\sqrt{2}}$ 与 Ramanujan 近似整数 $e^{\pi\sqrt{163}}$ 的 $|\ln\alpha|$ 线性型规模。
- TODO（习题，对应 `_sol_09.tex`）：(1) 易：用连分数证明任意满足 $|\alpha - p/q| < \frac{1}{2q^2}$ 的有理数必为 $\alpha$ 的渐近分数；(2) 易：构造 Liouville 常数并证明其无理度 $\mu = \infty$；(3) 中：验证 $x^2 - 61y^2 = 1$ 的最小正整数解（$x=1766319049$）；(4) 中：用 Thue 方程结合 Roth 定理证明 $x^3 - 2y^3 = k$ 至多有限整解；(5) 难：证明 Hermite–Lindemann 定理（用带积分余项辅助多项式构造非零整数矛盾）；(6) 编：编写脚本在 $q \le 10^5$ 检验 $\sqrt[3]{2}$ 与 $\pi$ 的最佳有理逼近品质 $-\ln|\alpha - p/q|/\ln q$。
