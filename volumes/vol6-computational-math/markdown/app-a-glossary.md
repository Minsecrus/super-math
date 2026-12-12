# 附录 A 核心术语与结论速查

## 误差、自动微分与数值线性代数

**后向误差**（Backward error）　第 1 章

前向误差受条件数与后向误差共同控制。

**最优低秩逼近**（Best low-rank approximation）　第 2 章

截断奇异值分解在谱范数下达到最小误差。

**能量范数**（Energy norm）　第 3 章

共轭梯度法的误差可由极小极大多项式控制。

**随机值域逼近**（Randomized range finding）　第 4 章

高斯过采样使平均投影误差受尾部奇异值控制。

## 函数逼近与快速变换

**等振荡**（Equioscillation）　第 5 章

首一多项式的最小一致范数由交替极值决定。

**零空间性质**（Null space property）　第 6 章

零空间向量在任意稀疏支撑上的质量须少于一半。

## 微分方程数值解与高维积分

**绝对稳定域**（Absolute stability region）　第 7 章

稳定的振子离散化可精确保持修正二次型。

**数值通量**（Numerical flux）　第 8 章

迎风法的稳定区间由传播方向和网格速度共同决定。

**Galerkin 正交性**（Galerkin orthogonality）　第 9 章

离散误差受最佳逼近控制，转置求解给出目标灵敏度。

**多层蒙特卡洛**（Multilevel Monte Carlo）　第 10 章

层间样本数按方差与成本比的平方根分配。

## 凸分析、优化与序列决策

**对偶间隙**（Duality gap）　第 11 章

原始和对偶可行值之差控制最优性误差。

**镜像下降**（Mirror descent）　第 12 章

有界梯度和有界直径给出平方根量级的累积遗憾。

**外梯度法**（Extragradient method）　第 13 章

双线性博弈中一次预测能改变迭代的稳定性。

**Bellman 算子**（Bellman operator）　第 14 章

折扣因子给出值迭代的压缩率。

## 高维概率、推断与学习

**亚高斯尾界**（Sub-Gaussian tail bound）　第 15 章

有限点集降维所需维数只随点数的对数增长。

**细致平衡**（Detailed balance）　第 16 章

不变分布、混合速度与离散偏差须分别检查。

**熵正则传输**（Entropic transport）　第 17 章

正边缘与有限成本下的正则最优计划可由核矩阵缩放得到。

**Fisher 信息**（Fisher information）　第 18 章

正则模型中无偏估计的方差受信息量约束。

**极小极大风险**（Minimax risk）　第 19 章

把估计转成检验可得与算法无关的风险下界。

**神经切线核**（Neural tangent kernel）　第 20 章

平方损失的输出动力学由参数 Jacobian 的 Gram 矩阵控制。
