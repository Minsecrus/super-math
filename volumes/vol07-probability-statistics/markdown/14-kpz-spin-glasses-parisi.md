# 第 14 章 KPZ 普适类与自旋玻璃：SK 模型与 Parisi 公式

> [!TIP] 非平衡界面生长与无序阻挫系统中的普适极值统计
> 本章汇聚当代概率统计物理两大巅峰：其一为 Kardar–Parisi–Zhang（KPZ）$1:2:3$ 普适类（TASEP、最后通过渗流 LPP、Airy$_2$ 线系综的布朗 Gibbs 性与 KPZ 固定点）；其二为无序自旋玻璃（Sherrington–Kirkpatrick 模型），以 Panchenko 讲义为主线展开 Guerra 高斯插值上界、Talagrand 对 Parisi 复本对称破缺公式的严格证明，以及 Ghirlanda–Guerra 恒等式推出超度量性的震撼定理。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 14.1 KPZ 方程、TASEP 与 Airy 线系综

- TODO：KPZ 非线性随机界面方程 $\partial_t h = \frac{1}{2}\partial_x^2 h + \frac{1}{2}(\partial_x h)^2 + \xi$、$1:2:3$ 临界标度指数与 Cole–Hopf 变换至乘性随机热方程（衔接第 9 章正则性结构）。
- TODO：TASEP、指数/几何最后通过渗流（LPP）、RSK 对应（回调卷四·第 19 章！）与 Johansson 定理（涨落收敛至第 11 章 Tracy–Widom $F_2$）。
- TODO：Corwin–Hammond KPZ/Airy 线系综（非交布朗 Gibbs 重采样性质）与 Matetski–Quastel–Remenik KPZ 固定点转移核（回调卷八·第 3 章可积系统）。

## 14.2 SK 自旋玻璃：Guerra 插值与 Parisi 公式

- TODO：Sherrington–Kirkpatrick（SK）哈密顿量 $H_N(\sigma) = \frac{1}{\sqrt{N}}\sum g_{ij}\sigma_i\sigma_j$、退火 vs 淬火自由能（Jensen 间隙）与 Slepian–Kahane–Guerra 高斯分部积分插值。
- TODO：复本对称（RS）解为何在低温度（AT 线）给出负熵而崩溃；Guerra–Toninelli 次可加性证自由能热力学极限存在与 Guerra 复本对称破缺（RSB）上界。
- TODO：Parisi 泛函（Ruelle 概率级联 RPC 表示）与 Talagrand 完整证明（含 Assmus/Panchenko 简化路线）。

## 14.3 Ghirlanda–Guerra 恒等式与超度量性

- TODO：重叠分布 $R_{12} = \frac{1}{N}\sigma^1\cdot\sigma^2$、Aizenman–Contucci 随机稳定性与 Ghirlanda–Guerra 恒等式（通过微扰 $p$-自旋项获得）。
- TODO：Panchenko 定理完整逻辑：Ghirlanda–Guerra $\implies$ 重叠矩阵满足超度量不等式 $R_{13} \ge \min(R_{12}, R_{23})$（树状状态空间层级！）并推出 Parisi 公式的简洁重构。
- TODO：与随机 $k$-SAT / 社区检测 / 稀疏图极大割（AMP 算法，衔接卷十·第 15 章）的联系。

## 14.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy) (a) 模拟 2D 指数 LPP（$N = 400$）与 1D TASEP 阶梯初值，验证极限形状 $\sqrt{x}+\sqrt{y}$ 与涨落方差 $N^{2/3}$ 分布匹配 Tracy–Widom $F_2$；(b) 对 $N=14$ 的 SK 自旋玻璃精确枚举基态与低温 Gibbs 采样，绘制重叠分布 $P(R_{12})$ 与三元组超度量性违背率。
- TODO（习题，对应 `_sol_14.tex`）：(1) 易：对随机热方程 $\partial_t Z = \frac{1}{2}\partial_x^2 Z + Z\xi$ 作形式 Cole–Hopf 变换 $h = \ln Z$ 推导 KPZ 方程；(2) 易：计算 SK 模型的退火自由能 $\frac{1}{N}\ln\mathbb{E}[Z_N] = \ln 2 + \beta^2/4$ 并指出高温精确性与低温负熵灾难；(3) 中：验证高斯分部积分引理 $\mathbb{E}[g f(g)] = \mathbb{E}[f'(g)]$ 推出 Guerra 插值自由能导数；(4) 中：用 Ruelle 概率级联的 Dirichlet/Poisson–Dirichlet 性质说明其重叠分布恰为台阶分布；(5) 难：证明 2-RSB 高斯插值在 SK 模型中严格优于 RS 自由能上界（AT 线以下）；(6) 编：验证 $N=200$ 的 1D 指数 LPP 界面相关性满足 Airy$_2$ 标度律 $t^{2/3}$。
