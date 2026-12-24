# 第 15 章 因果推断：潜在结果框架、结构因果图与不变预测

> [!TIP] 从观察性条件分布跃迁至干预分布与反事实识别
> 本章将第 5 章传统统计推断（描述关联 ${\mathbb{P}}(Y\mid X)$）严格提升到因果层级（干预 ${\mathbb{P}}(Y\mid do(X))$ 与反事实）：融合 Rubin 潜在结果框架（倾向得分、双重稳健 AIPW、工具变量与断点回归）、Pearl DAG 结构因果模型（d-分离与 $do$-演算完备性）、半参数影响函数/Double ML，以及跨环境不变因果预测（ICP）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 15.1 潜在结果、可识别性与准实验方法

- TODO：Neyman–Rubin 潜在结果 $(Y(0), Y(1))$、因果推断根本困境、SUTVA 一致性、条件可忽略性（Unconfoundedness）与重叠假设（Positivity）。
- TODO：倾向得分定理（Rosenbaum–Rubin）、逆概率加权（IPW）、增广逆概率加权双重稳健估计量（AIPW，只要结果模型或倾向模型其一正确即一致！）。
- TODO：非随机化混淆处理：工具变量（IV / Wald 估计与 Angrist–Imbens–Rubin LATE）、双重差分（DID）与断点回归（RDD）。

## 15.2 结构因果图（DAG）、$do$-演算与反事实

- TODO：结构因果模型（SCM）、d-分离（碰撞节点 Collider 陷阱 vs 混杂/中介！）、马尔可夫兼容性。
- TODO：后门（Back-door）与前门（Front-door）调整公式；Pearl $do$-演算三条规则与 Huang–Valtorta/Shpitser–Pearl 完备识别算法（含 ID 算法判据）。
- TODO：Pearl 三阶因果梯（关联 $\to$ 干预 $\to$ 反事实 Abduction–Action–Prediction）、辛普森悖论本质与 Rosenbaum 灵敏度分析。

## 15.3 半参数有效界、Double ML 与不变因果预测

- TODO：有效影响函数（EIF）与半参数 Cramér–Rao 方差下界（衔接第 5 章）；AIPW 的 Neyman 正交性与 Chernozhukov 等双重/去偏机器学习（DML 交叉拟合使非参数 ML  nuisance 仅需 $o(n^{-1/4})$ 速率！）。
- TODO：Peters–Bühlmann–Meinshausen 不变因果预测（ICP）：利用多环境干预下真因果机制的条件分布不变性给出置信因果父节点集合（与分布外泛化稳健性接口）。

## 15.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 实现合成强混杂非线性数据上的 naive 回归、IPW、结果回归、AIPW 与交叉拟合 DML 估计量对照（验证单项模型误设时 AIPW 仍无偏且呈现 $n^{-1/2}$ 收敛）；(b) 实现 DAG d-分离算法与最小后门调整集枚举器，并演示错误控制碰撞节点（Berkson 悖论）引发虚假负相关。
- TODO（习题，对应 `_sol_15.tex`）：(1) 易：构造显式数值辛普森悖论并分别按“混杂”与“中介”两种因果图给出正确效应；(2) 易：证明 AIPW 估计量的双重稳健性（条件期望拆解）；(3) 中：验证前门调整公式（含不可观测混杂 $U$ 情形）；(4) 中：推导二元工具变量下 2SLS 恰好识别依从者局部平均处理效应（LATE）；(5) 难：证明部分线性模型 ATE 的有效影响函数与 Neyman 正交性消除一阶偏差；(6) 编：实现 4 环境合成 SCM 上的 ICP 不变性假设检验（残差跨环境 Chow/KS 检验）准确识别真因果父集。
