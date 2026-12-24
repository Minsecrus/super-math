# 第 18 章 生存分析、鞅残差估计与非参数贝叶斯（Dirichlet 过程）

> [!TIP] 删失计数过程的连续时间鞅推断与无限维概率测度先验
> 本章并置两套优美的无限维统计工具：前半以连续时间计数过程与 Doob–Meyer 分解（回调第 2 章）干净利落地建立右删失生存分析（Nelson–Aalen、Kaplan–Meier、Greenwood 方差、Log-rank 与 Cox 偏似然）；后半建立非参数贝叶斯核心（Dirichlet 过程、Stick-Breaking、CRP 与高斯过程）及后验一致性与收缩率理论（Doob/Schwartz/GGV 定理与无限维 BvM 失效边界）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 18.1 计数过程鞅与右删失生存分析

- TODO：独立右删失、风险函数 $h(t)$、计数过程 $N(t)$ 与补偿子 $A(t) = \int_0^t Y(s)h(s)\,\mathrm{d} s$（$M = N - A$ 为鞅！）。
- TODO：Nelson–Aalen 累加风险估计、Kaplan–Meier（KM）乘积限估计（Duhamel 等式证明其为鞅积分）、Rebolledo 鞅 CLT 导出 Greenwood 方差与 Log-rank 检验。
- TODO：Cox 比例风险模型、偏似然（Partial Likelihood）的得分鞅性质与 Andersen–Gill 一致性/渐近正态性证明主干。

## 18.2 Dirichlet 过程与完全随机测度

- TODO：Ferguson Dirichlet 过程 $\mathrm{DP}(\alpha, G_0)$ 公理（有限维 Dirichlet 边际相容）、几乎必然离散性陷阱与共轭后验更新规则。
- TODO：Sethuraman 断棍构造（Stick-Breaking）、Blackwell–MacQueen P\'olya 坛与中餐馆过程（CRP，回调第 8 章 Ewens 抽样）、DP 混合密度模型（DPMM）及 Pitman–Yor 幂律推广。

## 18.3 非参数贝叶斯后验一致性与收缩率

- TODO：Doob 一致性定理（$\Pi$-a.s. 却可能漏掉真参数！）与 Freedman 零一致性反例；Schwartz 定理（KL 邻域正先验质量 + 一致指数检验 $\implies$ 强一致性）。
- TODO：Ghosal–Ghosh–van der Vaart（GGV）后验收缩率一般定理（覆盖数熵 + KL 球质量 + 筛集补集概率）；高斯过程先验与 RKHS 集中函数（回调卷十·第 6 章）及无限维 Bernstein–von Mises 失效警示。

## 18.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 实现带右删失的 Kaplan–Meier 曲线、Greenwood 置信带、Log-rank 检验与 Cox 偏似然 Newton 求解器；(b) 实现 DP 混合高斯模型（DPMM）Collapsed Gibbs 采样器（基于 CRP 条件分布）自动推断未知簇个数。
- TODO（习题，对应 `_sol_18.tex`）：(1) 易：验证无删失时 Kaplan–Meier 精确退化为经验生存函数 $1 - \widehat{F}_n(t)$；(2) 易：算 $\mathrm{DP}(\alpha, G_0)$ 中前 $n$ 个样本中期望出现不同取值个数 $\sum_{i=1}^n \frac{\alpha}{\alpha+i-1} \approx \alpha\ln n$；(3) 中：证明 $\mathrm{DP}$ 后验均值为先验 $G_0$ 与经验测度 $\mathbb{P}_n$ 的精确凸组合；(4) 中：用 Duhamel 恒等式表达 $\widehat{S}_{\mathrm{KM}}(t) - S(t)$ 为随机鞅积分；(5) 难：证明若 $\Pi$ 满足 KL 支撑条件且先验赋予 $\varepsilon_n$-KL 球足够质量，则后验在 Hellinger 距离下以速率 $\varepsilon_n$ 收缩（GGV 核心步骤）；(6) 编：在模拟指数+Weibull 删失数据上实测 KM vs Cox 在违背比例风险假设时的偏差。
