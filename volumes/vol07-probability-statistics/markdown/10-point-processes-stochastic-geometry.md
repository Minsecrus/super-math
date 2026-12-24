# 第 10 章 点过程、行列式点过程（DPP）与随机几何

> [!TIP] 研究高维空间随机散点、排斥相关结构与几何覆盖相变
> 本章将随机变量推广到随机测度与空间点构型：系统建立一般点过程与 Palm 条件理论（Campbell/Mecke 公式、Malliavin–Stein 逼近接口），深入具备超均匀排斥性的行列式点过程（DPP，直通随机矩阵与组合生成树）与积和式点过程（PPP），最后衔接计算几何（卷五·第 20 章）建立 Poisson–Voronoi 镶嵌、布尔模型连续渗流与随机几何图连通阈值。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 10.1 一般点过程、Poisson 过程与 Palm 理论

- TODO：局部有限计数测度、Laplace 泛函与空隙概率（Rényi 定理）；$k$-阶相关（联合强度）函数 $\rho_k$。
- TODO：Campbell 公式、Mecke 刻画定理、Palm 测度（“以典型点为中心看到的点构型”）与 Slivnyak–Mecke 定理（Poisson 点过程特有无记忆不变性）；Wiener–It\^o 混沌与 Malliavin–Stein 正态逼近概览。

## 10.2 行列式点过程（DPP）与超均匀性

- TODO：Macchi–Soshnikov 定理（$0 \preceq K \preceq I$ 核充要存在性）、DPP 负关联性与排斥特征（对相关函数 $g(r) < 1$）。
- TODO：三大经典 DPP：有限图均匀生成树（UST，基尔霍夫矩阵树定理）、Ginibre 复平面特征值系综、圆周酉群 CUE 与正交多项式核（直连第 11 章）；积和式点过程（PPP，对应玻色聚束正相关）。

## 10.3 随机几何：镶嵌、布尔模型与随机几何图

- TODO：Poisson–Voronoi 与 Delaunay 镶嵌平均特征（Mecke 公式算 2D 平均边数 $6$、面积、周长；衔接卷五·第 20 章）。
- TODO：Poisson 超平面过程与 Buffon 投针/Crofton 积分几何公式；布尔模型 Minkowski 泛函、连续渗流阈值与随机几何图（RGG）连通尖锐阈值 $\pi r^2 n = \ln n$。

## 10.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 实现 Hough–Krishnapur–Peres–Vir\'ag 精确有限 DPP 采样算法（投影核分解 + 逐步条件化），在二维网格上对比 Poisson、DPP 与 Ginibre 点云的 Ripley $K$-函数与超均匀方差标度（$\mathrm{Var}(N(B_R)) \propto R$ vs Poisson 的 $R^2$）；(b) 计算 2D 环面 Poisson–Voronoi 单元边数直方图验证期望为 $6$。
- TODO（习题，对应 `_sol_10.tex`）：(1) 易：用 Mecke/Slivnyak 公式算 2D 齐次 Poisson 点过程最近邻距离 Rayleigh 分布；(2) 易：证有限投影 DPP（特征值全为 $0/1$）的点总数必恒等于 $\operatorname{rank}(K)$；(3) 中：验证 $n$-维 Ginibre 特征值联合密度恰为核 $K(z,w)=\frac{1}{\pi}e^{-(|z|^2+|w|^2)/2}\sum_{j=0}^{n-1}\frac{(z\bar{w})^j}{j!}$ 对应的 DPP；(4) 中：用 Euler 公式（$V-E+F=2$）结合 Mecke 公式严格证明 2D Poisson–Voronoi 典型胞腔平均边数为 $6$；(5) 难：证明随机几何图在 2D 单位环面上的孤立点消失与全图连通性同阈 $\pi r_n^2 = (\ln n + c)/n$；(6) 编：采样 $100\times 100$ 网格上 2D Ginibre 截断特征值并绘出圆盘定律边缘排斥现象。
